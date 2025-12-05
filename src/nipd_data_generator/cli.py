"""CLI scaffolding for directly manipulating 1kGP-derived VCF slices."""

import json
from pathlib import Path
from typing import Literal
import urllib.request

from rich.console import Console
from rich.progress import Progress
import typer

from . import panel_utils

app = typer.Typer(
    help=(
        "Prototype CLI for NIPD simulations using 1kGP high-coverage phased panels.\n"
        "Primary data source: Byrska-Bishop et al., Cell 2022 (PMID: 36055201)."
    )
)
console = Console()

SUPER_POP_DESCRIPTIONS: dict[str, tuple[str, str]] = {
    "AFR": (
        "African",
        "AFR=African super-population;YRI=Yoruba in Ibadan, Nigeria;LWK=Luhya in Webuye, Kenya;GWD=Gambian in Western Divisions;MSL=Mende in Sierra Leone;ESN=Esan in Nigeria;ACB=African Caribbeans in Barbados;ASW=African Ancestry in SW USA",
    ),
    "AMR": (
        "Admixed American",
        "AMR=Admixed American super-population;CLM=Colombian in Medellín, Colombia;PUR=Puerto Rican in Puerto Rico;MXL=Mexican Ancestry in Los Angeles, USA;PEL=Peruvian in Lima, Peru",
    ),
    "EAS": (
        "East Asian",
        "EAS=East Asian super-population;CHB=Han Chinese in Beijing, China;CHS=Southern Han Chinese;CDX=Chinese Dai in Xishuangbanna, China;KHV=Kinh in Ho Chi Minh City, Vietnam;JPT=Japanese in Tokyo, Japan",
    ),
    "EUR": (
        "European",
        "EUR=European super-population;CEU=Utah residents with Northern/Western European ancestry;GBR=British in England and Scotland;FIN=Finnish in Finland;IBS=Iberian populations in Spain;TSI=Toscani in Italy",
    ),
    "SAS": (
        "South Asian",
        "SAS=South Asian super-population;GIH=Gujarati Indian in Houston, USA;PJL=Punjabi in Lahore, Pakistan;BEB=Bengali in Bangladesh;STU=Sri Lankan Tamil in the UK;ITU=Indian Telugu in the UK",
    ),
}


def _expand_key_groups() -> tuple[str, ...]:
    """Flatten super-population metadata into an ordered tuple of labels."""
    labels: list[str] = []
    for _, entries in SUPER_POP_DESCRIPTIONS.values():
        labels.extend(item.split("=", 1)[0] for item in entries.split(";"))
    return tuple(labels)


KEY_GROUPS = _expand_key_groups()
GENE_DESCRIPTIONS: dict[str, str] = {
    "FGFR2": "Fibroblast growth factor receptor 2",
    "CYP21A2": "21-hydroxylase (congenital adrenal hyperplasia)",
    "FGFR3": "Fibroblast growth factor receptor 3",
    "CFTR": "Cystic fibrosis transmembrane conductance regulator",
    "GCK": "Glucokinase",
    "RB1": "Retinoblastoma-associated protein",
    "SMN1": "Survival motor neuron 1",
}
GENE_CHOICES = tuple(GENE_DESCRIPTIONS.keys())


# TODO
def validate_key_group(value: str | None) -> str | None:
    """Ensure population selections align with 1000G group labels."""
    if value is None or value in KEY_GROUPS:
        return value
    raise typer.BadParameter(f"Key group must be one of: {', '.join(KEY_GROUPS)}")


# TODO
def validate_genes(value: str | None) -> str | None:
    """Ensure gene selections align with supported targets."""
    if value is None:
        return None
    selections = [item.strip().upper() for item in value.split(",") if item.strip()]
    invalid = [gene for gene in selections if gene not in GENE_DESCRIPTIONS]
    if invalid:
        raise typer.BadParameter(f"Genes must be chosen from: {', '.join(GENE_CHOICES)}")
    return ",".join(selections)


# TODO
def _pretty_print_key_groups() -> None:
    """Render key groups grouped by super-population."""
    for super_code, (label, entries) in SUPER_POP_DESCRIPTIONS.items():
        console.print(f"[bold]{label} ({super_code})[/]")
        for item in entries.split(";"):
            code, description = item.split("=", 1)
            console.print(f"  - [cyan]{code.strip()}[/]: {description.strip()}")


@app.command()
def list_key_groups() -> None:
    """Display supported 1000G population key groups."""
    _pretty_print_key_groups()


@app.command()
def list_genes() -> None:
    """Display supported gene targets."""
    console.print("[bold]Supported gene targets:[/]")
    for symbol, description in GENE_DESCRIPTIONS.items():
        console.print(f" - [green]{symbol}[/]: {description}")


@app.command()
def gene_chromosome_map() -> None:
    """Display the gene-to-chromosome lookup table for 1kGP panel downloads."""
    console.print("[bold cyan]Gene to Chromosome Mapping (1kGP High-Coverage Panel)[/]")
    console.print("\n[bold]1kGP Base URL:[/]")
    console.print(f"  [cyan]{panel_utils.IKGP_BASE_URL}[/]")
    console.print("\n[bold]Supported Genes:[/]")
    for gene in sorted(GENE_CHOICES):
        chrom = panel_utils.get_chromosome_for_gene(gene)
        description = GENE_DESCRIPTIONS.get(gene, "")
        if chrom:
            url = panel_utils.build_1kgp_vcf_url(chrom)
            # Extract just the filename from the full URL
            filename = url.replace(panel_utils.IKGP_BASE_URL, "")
            console.print(f"  [green]{gene:12}[/] -> [cyan]{chrom:6}[/]  {description}")
            console.print(f"              File: [yellow]{filename}[/]")
        else:
            console.print(f"  [red]{gene:12}[/] -> [yellow]Unknown[/]  {description}")
    console.print("\n[bold]Usage:[/]")
    console.print("  Use 'download-all-panels' to automatically download all required chromosomes")


@app.command()
def recombination_info() -> None:
    """Display information about the simplified recombination model."""
    console.print("[bold cyan]Recombination Model Information[/]")
    console.print("\n[bold]Current Model:[/]")
    console.print("  - Simplified independent recombination model")
    console.print("  - By default: No recombination (child inherits intact haplotypes from both parents)")
    console.print("  - With --force-recombination: At least one crossover event per parent at random positions")
    console.print("\n[bold]Behavior:[/]")
    console.print("  - Paternal and maternal recombination occur independently")
    console.print("  - Each parent's gamete undergoes recombination separately")
    console.print("  - Child inherits one recombined haplotype from each parent")
    console.print("  - If force_recombination flag is set, each parent's haplotype flips at crossover(s)")
    console.print("  - Crossover positions are randomly sampled independently for each parent within the region")
    console.print("\n[bold]Simulation Metadata:[/]")
    console.print("  - VCFs include .simulation_metadata.txt files with all simulation parameters")
    console.print(
        "  - Metadata includes: recombination info, NIPD parameters, paternal and maternal crossover positions"
    )


@app.command("download-all-panels")
def download_all_panels(
    bed_file: str | None = typer.Option(
        None,
        "--bed-file",
        exists=True,
        file_okay=True,
        dir_okay=False,
        readable=True,
        help="BED file enumerating gene intervals (auto-selected by build if not provided).",
    ),
    reference_build: Literal["GRCh37", "GRCh38", "T2T-CHM13"] = typer.Option(
        "GRCh38", "--build", "--reference-build", help="Reference genome selection."
    ),
    cache_dir: str = typer.Option(
        "data/gene_panels",
        "--cache-dir",
        help="Local directory for cached per-gene BCF slices.",
    ),
    download_dir: str = typer.Option(
        "data/raw_panels",
        "--download-dir",
        help="Directory for downloaded chromosome VCFs.",
    ),
    no_cache: bool = typer.Option(
        False,
        "--no-cache",
        help="Force regeneration of gene BCFs even if cached.",
    ),
) -> None:
    """Download and cache all required chromosome VCFs based on genes in BED file."""
    # Convert string paths to Path objects
    cache_dir_path = Path(cache_dir)
    download_dir_path = Path(download_dir)
    # Auto-select BED file based on reference build if not provided
    if bed_file is None:
        bed_file_path = panel_utils.get_bed_file_for_build(reference_build)
        console.print(f"[cyan]Using BED file for {reference_build}: {bed_file_path}[/]")
    else:
        bed_file_path = Path(bed_file)
    if not bed_file_path.exists():
        console.print(f"[red]Error: BED file not found: {bed_file_path}[/]")
        raise typer.Exit(1)
    console.print("[bold cyan]Analyzing BED file to determine required chromosomes...[/]")
    # Get chromosomes from BED file
    chromosomes = panel_utils.get_required_chromosomes_from_bed(bed_file_path)
    if not chromosomes:
        console.print("[red]Error: No chromosomes found in BED file.[/]")
        raise typer.Exit(1)
    console.print(f"[green]Found {len(chromosomes)} unique chromosome(s): {', '.join(sorted(chromosomes))}[/]")
    # Also check which genes are present
    gene_regions = panel_utils.load_gene_regions(bed_file_path)
    console.print(f"[cyan]Found {len(gene_regions)} gene(s) in BED file.[/]")
    download_dir_path.mkdir(parents=True, exist_ok=True)
    # Download and process each chromosome
    for chrom in sorted(chromosomes):
        console.print(f"\n[bold]Processing {chrom}...[/]")
        url = panel_utils.build_1kgp_vcf_url(chrom)
        download_path = download_dir_path / f"{chrom}.vcf.gz"
        console.print(f"[cyan]Downloading {chrom} from 1kGP...[/]")
        try:
            _download_and_cache_chromosome(
                url, download_path, bed_file_path, chrom, reference_build, cache_dir_path, no_cache
            )
        except Exception as e:
            console.print(f"[red]Error processing {chrom}: {e}[/]")
            continue
    console.print("\n[green]Completed processing all required chromosomes.[/]")


def _download_and_cache_chromosome(
    url: str,
    download_path: Path,
    bed_file: Path,
    chromosome: str,
    reference_build: str,
    cache_dir: Path,
    no_cache: bool,
) -> None:
    """Helper function to download and cache a single chromosome."""
    download_path.parent.mkdir(parents=True, exist_ok=True)
    # Download with progress bar
    with Progress() as progress:
        task_id = progress.add_task("Downloading", total=None)
        urllib.request.urlretrieve(
            url, download_path, lambda b, bs, ts: progress.update(task_id, completed=b * bs, total=ts)
        )
    console.print("[green]Download complete.[/]")
    # Cache per-gene BCFs
    gene_regions = panel_utils.load_gene_regions(bed_file, chromosome)
    console.print(f"[cyan]Caching gene BCFs for {chromosome}...[/]")
    built = 0
    for gene in GENE_CHOICES:
        intervals = gene_regions.get(gene)
        if not intervals:
            continue
        target = cache_dir / reference_build / gene / f"{gene}.bcf"
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists() and not no_cache:
            console.print(f"[yellow]Cache hit for {gene}; skipping[/]")
            continue
        console.print(f"[cyan]Caching {gene} -> {target}[/]")
        panel_utils.filter_vcf_by_regions(download_path, intervals, target, output_format="bcf")
        built += 1
    if built > 0:
        console.print(f"[green]Built {built} gene BCF cache files for {chromosome}.[/]")


@app.command("download-gene-panel")
def download_gene_panel(
    url: str = typer.Argument(..., help="Remote URL to a 1kGP chromosome VCF."),
    download_path: str = typer.Option(
        "panel.vcf.gz",
        "--output",
        help="Destination path for the downloaded multi-sample VCF.",
    ),
    bed_file: str | None = typer.Option(
        None,
        "--bed-file",
        exists=True,
        file_okay=True,
        dir_okay=False,
        readable=True,
        help="BED file enumerating gene intervals (auto-selected by build if not provided).",
    ),
    chromosome: str = typer.Option(
        ...,
        "--chrom",
        help="Chromosome label matching the remote VCF (e.g., chr10).",
    ),
    reference_build: Literal["GRCh37", "GRCh38", "T2T-CHM13"] = typer.Option(
        "GRCh38", "--build", "--reference-build", help="Reference genome selection."
    ),
    cache_dir: str = typer.Option(
        "data/gene_panels",
        "--cache-dir",
        help="Local directory for cached per-gene BCF slices.",
    ),
    no_cache: bool = typer.Option(
        False,
        "--no-cache",
        help="Force regeneration of gene BCFs even if cached.",
    ),
) -> None:
    """Download a chromosome VCF and cache per-gene BCF slices."""
    # Convert string paths to Path objects
    download_path_obj = Path(download_path)
    cache_dir_path = Path(cache_dir)
    # Auto-select BED file based on reference build if not provided
    if bed_file is None:
        bed_file_path = panel_utils.get_bed_file_for_build(reference_build)
        console.print(f"[cyan]Using BED file for {reference_build}: {bed_file_path}[/]")
    else:
        bed_file_path = Path(bed_file)
    if not bed_file_path.exists():
        console.print(f"[red]Error: BED file not found: {bed_file_path}[/]")
        raise typer.Exit(1)
    console.print(f"[cyan]Downloading panel from {url} -> {download_path_obj}[/]")
    download_path_obj.parent.mkdir(parents=True, exist_ok=True)

    def _report_hook(block_num: int, block_size: int, total_size: int) -> None:
        progress.update(task_id, completed=block_num * block_size, total=total_size)

    with Progress() as progress:
        task_id = progress.add_task("Downloading", total=None)
        urllib.request.urlretrieve(url, download_path_obj, lambda b, bs, ts: _report_hook(b, bs, ts))

    console.print("[green]Download complete.[/]")
    gene_regions = panel_utils.load_gene_regions(bed_file_path, chromosome)
    console.print(f"[cyan]Preparing cache in {cache_dir_path} for build {reference_build}[/]")
    built = 0
    for gene in GENE_CHOICES:
        intervals = gene_regions.get(gene)
        if not intervals:
            continue
        target = cache_dir_path / reference_build / gene / f"{gene}.bcf"
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists() and not no_cache:
            console.print(f"[yellow]Cache hit for {gene}; skipping[/]")
            continue
        console.print(f"[cyan]Caching {gene} -> {target}[/]")
        panel_utils.filter_vcf_by_regions(download_path_obj, intervals, target, output_format="bcf")
        built += 1
    if built == 0:
        console.print("[yellow]No genes required new caches for this chromosome.[/]")
    else:
        console.print(f"[green]Built {built} gene BCF cache files.[/]")


@app.command()
def requirements() -> None:
    """Outline the forthcoming CLI capabilities."""
    console.print("[bold cyan]Upcoming commands:[/] requirements, extract-panel-variants, assemble-nipd-vcf.")


@app.command("extract-panel-variants")
def extract_panel_variants(
    region: str = typer.Option("chr1:1-1000", "--region", help="Genomic interval."),
    reference_build: Literal["GRCh37", "GRCh38", "T2T-CHM13"] = typer.Option(
        "GRCh38", "--build", "--reference-build", help="Reference genome selection."
    ),
    genes: str | None = typer.Option(
        None,
        "--genes",
        callback=validate_genes,
        help=f"Comma-separated gene symbols (choices: {', '.join(GENE_CHOICES)}).",
    ),
    paternal_key_group: str | None = typer.Option(
        None,
        "--paternal-group",
        callback=validate_key_group,
        help=f"Population key group for paternal sample (choices: {', '.join(KEY_GROUPS)}).",
    ),
    maternal_key_group: str | None = typer.Option(
        None,
        "--maternal-group",
        callback=validate_key_group,
        help=f"Population key group for maternal sample (choices: {', '.join(KEY_GROUPS)}).",
    ),
    cache_dir: str = typer.Option(
        "data/gene_panels",
        "--cache-dir",
        help="Local directory for cached per-gene BCF slices.",
    ),
    output_dir: str = typer.Option(
        "data/extracted_variants",
        "--output-dir",
        help="Output directory for filtered VCFs.",
    ),
    metadata_file: str | None = typer.Option(
        None,
        "--metadata",
        help="Path to 1kGP sample metadata file (uses dummy data if not provided).",
    ),
    seed: int | None = typer.Option(
        None,
        "--seed",
        help="Random seed for reproducible sample selection.",
    ),
    force_recombination: bool = typer.Option(
        False,
        "--force-recombination",
        help="Force at least one crossover event in the region of interest.",
    ),
) -> None:
    """Extract variants from cached per-gene BCF slices, filtered by key group and sex."""
    # Convert string paths to Path objects
    cache_dir_path = Path(cache_dir)
    output_dir_path = Path(output_dir)
    if genes is None:
        console.print("[red]Error: --genes is required.[/]")
        raise typer.Exit(1)
    gene_list = [g.strip().upper() for g in genes.split(",") if g.strip()]
    console.print(f"[cyan]Locating cached BCFs for {len(gene_list)} gene(s) on {reference_build}...[/]")
    found: list[Path] = []
    missing: list[str] = []
    for gene in gene_list:
        cached = panel_utils.locate_cached_bcf(gene, reference_build, cache_dir_path)
        if cached:
            found.append(cached)
            console.print(f"[green]Found cache for {gene}: {cached}[/]")
        else:
            missing.append(gene)
    if missing:
        console.print(
            f"[red]Missing cached BCFs for: {', '.join(missing)}[/]"
            f"\n[yellow]Run download-gene-panel first to populate the cache.[/]"
        )
        raise typer.Exit(1)
    output_dir_path.mkdir(parents=True, exist_ok=True)
    metadata_file_path = Path(metadata_file) if metadata_file else None
    metadata = panel_utils.load_sample_metadata(metadata_file_path)
    console.print(f"[cyan]Loaded metadata for {len(metadata)} samples.[/]")
    selected_samples: dict[str, dict[str, str]] = {}
    for cached_bcf in found:
        gene = cached_bcf.parent.name
        console.print(f"[cyan]Processing {gene}...[/]")
        available_samples = panel_utils.extract_sample_names(cached_bcf)
        console.print(f"[yellow]Found {len(available_samples)} samples in {gene} BCF.[/]")
        selected_samples[gene] = {}
        if paternal_key_group:
            paternal_filtered = output_dir_path / f"{gene}.paternal_filtered.vcf.gz"
            console.print(f"[cyan]Filtering paternal samples (group: {paternal_key_group})...[/]")
            panel_utils.filter_vcf_by_metadata(cached_bcf, metadata, (paternal_key_group,), "male", paternal_filtered)
            paternal_samples = panel_utils.extract_sample_names(paternal_filtered)
            if paternal_samples:
                paternal_selected = panel_utils.sample_single_vcf(
                    paternal_filtered,
                    paternal_samples,
                    seed,
                    output_dir_path / f"{gene}.paternal.vcf.gz",
                )
                selected_samples[gene]["paternal"] = paternal_selected
                console.print(f"[green]Selected paternal sample: {paternal_selected}[/]")
            else:
                console.print(f"[red]No paternal samples found for {paternal_key_group}[/]")
        if maternal_key_group:
            maternal_filtered = output_dir_path / f"{gene}.maternal_filtered.vcf.gz"
            console.print(f"[cyan]Filtering maternal samples (group: {maternal_key_group})...[/]")
            panel_utils.filter_vcf_by_metadata(cached_bcf, metadata, (maternal_key_group,), "female", maternal_filtered)
            maternal_samples = panel_utils.extract_sample_names(maternal_filtered)
            if maternal_samples:
                maternal_selected = panel_utils.sample_single_vcf(
                    maternal_filtered,
                    maternal_samples,
                    seed,
                    output_dir_path / f"{gene}.maternal.vcf.gz",
                )
                selected_samples[gene]["maternal"] = maternal_selected
                console.print(f"[green]Selected maternal sample: {maternal_selected}[/]")
            else:
                console.print(f"[red]No maternal samples found for {maternal_key_group}[/]")
        # Create trio VCF if both parents are available
        if "paternal" in selected_samples[gene] and "maternal" in selected_samples[gene]:
            paternal_vcf = output_dir_path / f"{gene}.paternal.vcf.gz"
            maternal_vcf = output_dir_path / f"{gene}.maternal.vcf.gz"
            child_vcf = output_dir_path / f"{gene}.child.vcf.gz"
            trio_vcf = output_dir_path / f"{gene}.trio.vcf.gz"
            console.print(f"[cyan]Creating child VCF for {gene} with recombination...[/]")
            if force_recombination:
                console.print("[yellow]Forcing at least one crossover event per parent.[/]")
            paternal_crossovers, maternal_crossovers = panel_utils.create_child_vcf_simple(
                paternal_vcf, maternal_vcf, child_vcf, reference_build, seed, force_recombination
            )
            if paternal_crossovers or maternal_crossovers:
                if paternal_crossovers:
                    console.print(
                        f"[green]Paternal recombination: {len(paternal_crossovers)} crossover(s) at "
                        f"positions {', '.join(str(pos) for pos in paternal_crossovers)}[/]"
                    )
                else:
                    console.print("[yellow]No paternal recombination (intact paternal haplotype).[/]")
                if maternal_crossovers:
                    console.print(
                        f"[green]Maternal recombination: {len(maternal_crossovers)} crossover(s) at "
                        f"positions {', '.join(str(pos) for pos in maternal_crossovers)}[/]"
                    )
                else:
                    console.print("[yellow]No maternal recombination (intact maternal haplotype).[/]")
                metadata_file = child_vcf.with_suffix(child_vcf.suffix + ".simulation_metadata.txt")
                if metadata_file.exists():
                    console.print(f"[yellow]Simulation metadata saved to {metadata_file}[/]")
            else:
                console.print(
                    "[yellow]No recombination applied (child inherits intact haplotypes from both parents).[/]"
                )
            console.print(f"[cyan]Assembling trio VCF for {gene}...[/]")
            panel_utils.assemble_trio_vcf(paternal_vcf, maternal_vcf, child_vcf, trio_vcf)
            console.print(f"[green]Trio VCF written to {trio_vcf}[/]")
    if selected_samples:
        samples_file = output_dir_path / "selected_samples.json"
        samples_file.write_text(json.dumps(selected_samples, indent=2), encoding="utf-8")
        console.print(f"[green]Selected sample IDs saved to {samples_file}[/]")


@app.command("assemble-nipd-vcf")
def assemble_nipd_vcf(
    region: str = typer.Option("chr1:1-1000", "--region", help="Genomic interval."),
    fetal_fraction: float = typer.Option(0.1, "--ff", help="Fetal fraction estimate."),
    noise: float = typer.Option(0.01, "--noise", help="Sequencing noise level."),
    reference_build: Literal["GRCh37", "GRCh38", "T2T-CHM13"] = typer.Option(
        "GRCh38", "--build", "--reference-build", help="Reference genome selection."
    ),
    genes: str | None = typer.Option(
        None,
        "--genes",
        callback=validate_genes,
        help=f"Comma-separated gene symbols (choices: {', '.join(GENE_CHOICES)}).",
    ),
    paternal_key_group: str | None = typer.Option(
        None,
        "--paternal-group",
        callback=validate_key_group,
        help=f"Population key group driving paternal haplotype choice (choices: {', '.join(KEY_GROUPS)}).",
    ),
    maternal_key_group: str | None = typer.Option(
        None,
        "--maternal-group",
        callback=validate_key_group,
        help=f"Population key group driving maternal haplotype choice (choices: {', '.join(KEY_GROUPS)}).",
    ),
    trio_dir: str = typer.Option(
        "data/extracted_variants",
        "--trio-dir",
        help="Directory containing trio VCFs from extract-panel-variants.",
    ),
    output_dir: str = typer.Option(
        "data/nipd_mixtures",
        "--output-dir",
        help="Output directory for NIPD mixture VCFs.",
    ),
    mean_depth: int = typer.Option(
        150,
        "--mean-depth",
        help="Mean sequencing depth for simulated NIPD samples.",
    ),
    seed: int | None = typer.Option(
        None,
        "--seed",
        help="Random seed for reproducible NIPD mixture generation.",
    ),
    noise_profile: str | None = typer.Option(
        None,
        "--noise-profile",
        help="Path to JSON/TOML noise profile file with depth distributions, "
        "allele-bias parameters, and error rates per gene or assay.",
    ),
) -> None:
    """Assemble NIPD mixture VCFs from trio VCFs with specified fetal fraction and noise."""
    # Convert string paths to Path objects
    trio_dir_path = Path(trio_dir)
    output_dir_path = Path(output_dir)
    if genes is None:
        console.print("[red]Error: --genes is required.[/]")
        raise typer.Exit(1)
    gene_list = [g.strip().upper() for g in genes.split(",") if g.strip()]
    output_dir_path.mkdir(parents=True, exist_ok=True)
    # Load noise profile if provided
    noise_profile_dict = None
    if noise_profile:
        noise_profile_path = Path(noise_profile)
        if not noise_profile_path.exists():
            console.print(f"[red]Error: Noise profile not found: {noise_profile_path}[/]")
            raise typer.Exit(1)
        console.print(f"[cyan]Loading noise profile from {noise_profile_path}...[/]")
        noise_profile_dict = panel_utils.load_noise_profile(noise_profile_path)
        console.print("[green]Noise profile loaded successfully.[/]")
    console.print(
        f"[cyan]Creating NIPD mixtures for {len(gene_list)} gene(s) "
        f"with FF={fetal_fraction:.2f}, noise={noise:.3f}...[/]"
    )
    found_trios: list[Path] = []
    missing_trios: list[str] = []
    for gene in gene_list:
        trio_vcf = trio_dir_path / f"{gene}.trio.vcf.gz"
        if trio_vcf.exists():
            found_trios.append(trio_vcf)
            console.print(f"[green]Found trio VCF for {gene}: {trio_vcf}[/]")
        else:
            missing_trios.append(gene)
    if missing_trios:
        console.print(
            f"[red]Missing trio VCFs for: {', '.join(missing_trios)}[/]"
            f"\n[yellow]Run extract-panel-variants first to create trio VCFs.[/]"
        )
        raise typer.Exit(1)
    for trio_vcf in found_trios:
        gene = trio_vcf.stem.replace(".trio", "")
        nipd_output = output_dir_path / f"{gene}.nipd.ff{fetal_fraction:.2f}.vcf.gz"
        console.print(f"[cyan]Creating NIPD mixture for {gene}...[/]")
        # Get effective parameters (may be overridden by profile)
        effective_mean, effective_noise, _ = panel_utils.get_noise_parameters(
            gene, noise_profile_dict, mean_depth, noise
        )
        console.print(
            f"[yellow]Parameters: FF={fetal_fraction:.2f}, noise={effective_noise:.3f}, mean_depth={effective_mean}x[/]"
        )
        if noise_profile_dict:
            console.print(f"[cyan]Using noise profile parameters for {gene}[/]")
        panel_utils.create_nipd_mixture_vcf(
            trio_vcf,
            nipd_output,
            fetal_fraction,
            noise,
            mean_depth,
            seed,
            noise_profile_dict,
            gene,
        )
        console.print(f"[green]NIPD mixture VCF written to {nipd_output}[/]")
        metadata_file = nipd_output.with_suffix(nipd_output.suffix + ".simulation_metadata.txt")
        if metadata_file.exists():
            console.print(f"[cyan]Simulation metadata saved to {metadata_file}[/]")
    console.print(f"[green]Created {len(found_trios)} NIPD mixture VCF(s) in {output_dir_path}[/]")


def main() -> None:
    """Invoke the Typer application."""
    app()


if __name__ == "__main__":
    main()
